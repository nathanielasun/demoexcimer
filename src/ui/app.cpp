#include "demoexcimer/ui/app.h"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

#include <ctime>

#include <FL/Fl.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Native_File_Chooser.H>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/bench/benchmark.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/ui/labels.h"
#include "demoexcimer/simulation.h"
#include "demoexcimer/ui/species_panel.h"
#include "demoexcimer/ui/view.h"
#include "demoexcimer/core/species.h"

#include <cstdint>

namespace demoexcimer {

namespace {

void refresh_view_controls(App* app);

int species_layer_index_for_widget(const App* app, const Fl_Widget* widget) {
    if (!app || !widget) {
        return -1;
    }
    for (int s = 0; s < kSpeciesCount; ++s) {
        if (app->species_layer_checks[static_cast<std::size_t>(s)] == widget) {
            return s;
        }
    }
    return -1;
}

void refresh_species_panel_if_visible(App* app) {
    if (!app || !app->view || !app->species_panel || !app->species_panel->visible()) {
        return;
    }
    app->species_panel->update_from(
        app->view->simulation(),
        app->view->view_params(),
        app->view->last_drawn_particles(),
        app->view->last_total_particles());
}

class SplitLayout : public Fl_Group {
public:
    SplitLayout(int x, int y, int w, int h, App& app)
        : Fl_Group{x, y, w, h}, app_{app}
    {}

    void resize(int x, int y, int w, int h) override {
        Fl_Group::resize(x, y, w, h);
        apply_layout();
    }

    void apply_layout() {
        if (!app_.view || !app_.controls) {
            return;
        }
        const int pw = std::min(std::max(200, app_.panel_width), std::max(1, w() - 1));
        const int view_w = std::max(1, w() - pw);
        app_.view->resize(x(), y(), view_w, h());
        app_.controls->resize(x() + view_w, y(), pw, h());
        app_.controls->redraw();
    }

private:
    App& app_;
};

void set_status(App* app, const std::string& message) {
    if (app->status_box) {
        app->status_box->copy_label(message.c_str());
        app->status_box->redraw();
    }
}

void set_hdf5_progress(App* app, const std::string& message) {
    if (app->hdf5_progress_box) {
        app->hdf5_progress_box->copy_label(message.c_str());
        app->hdf5_progress_box->redraw();
    }
}

void set_hdf5_progress_value(App* app, double percent) {
    if (app->hdf5_progress) {
        app->hdf5_progress->value(clamp_value(percent, 0.0, 100.0));
        app->hdf5_progress->redraw();
    }
}

bool parse_double_text(const char* text, double& out) {
    if (text == nullptr) return false;
    errno = 0;
    char* end = nullptr;
    const double value = std::strtod(text, &end);
    while (end && *end == ' ') ++end;
    if (end == text || (end && *end != '\0') || errno == ERANGE || !is_finite(value)) {
        return false;
    }
    out = value;
    return true;
}

bool parse_int_text(const char* text, int& out) {
    if (text == nullptr) return false;
    errno = 0;
    char* end = nullptr;
    const long value = std::strtol(text, &end, 10);
    while (end && *end == ' ') ++end;
    if (end == text || (end && *end != '\0') || errno == ERANGE ||
        value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max()) {
        return false;
    }
    out = static_cast<int>(value);
    return true;
}

void set_input_value(Fl_Input* input, double value) {
    if (input) input->value(format_double(value, 10).c_str());
}

void set_input_value(Fl_Input* input, int value) {
    if (input) input->value(std::to_string(value).c_str());
}

void refresh_inputs(App* app) {
    auto& params = app->view->simulation().params;
    auto& plasma = app->view->simulation().plasma_params;

    set_input_value(app->seed_count_input, plasma.seed_particle_count);
    set_input_value(app->dt_input, plasma.dt_s);
    set_input_value(app->pressure_input, plasma.pressure_pa);
    set_input_value(app->gas_temperature_input, plasma.gas_temperature_k);
    set_input_value(app->domain_width_input, plasma.domain_width_um);
    set_input_value(app->domain_height_input, plasma.domain_height_um);
    set_input_value(app->grid_cols_input, plasma.grid_cols);
    set_input_value(app->grid_rows_input, plasma.grid_rows);
    set_input_value(app->poisson_iterations_input, plasma.poisson_iterations);
    set_input_value(app->poisson_sor_omega_input, plasma.poisson_sor_omega);
    set_input_value(app->slab_thickness_input, plasma.slab_thickness_um);
    set_input_value(app->seed_temperature_input, plasma.seed_electron_temperature_ev);
    set_input_value(app->superparticle_weight_input, plasma.superparticle_weight);
    set_input_value(app->microwave_frequency_input, plasma.microwave_frequency_hz);
    set_input_value(app->microwave_e0_input, plasma.microwave_e0_v_m);
    set_input_value(app->hdf5_window_input, plasma.hdf5_capture_window_s);
    set_input_value(app->hdf5_interval_input, plasma.hdf5_sample_interval_s);
    set_input_value(app->bounce_input, params.boundary_bounce);

    set_input_value(app->field_phase_input, params.field_phase);
    set_input_value(app->field_angle_input, params.field_angle);
    set_input_value(app->field_ellipticity_input, params.field_ellipticity);
    set_input_value(app->field_wave_number_input, params.field_wave_number);
    set_input_value(app->magnetic_bz_input, params.magnetic_bz);
    set_input_value(app->beam_waist_input, params.beam_waist_m);
    set_input_value(app->beam_center_x_input, params.beam_center_x_m);
    set_input_value(app->beam_center_y_input, params.beam_center_y_m);
    set_input_value(app->ebeam_power_input, params.ebeam_power_w);
    set_input_value(app->ebeam_radius_input, params.ebeam_radius_m);

    if (app->drive_mode_choice) {
        app->drive_mode_choice->value(static_cast<int>(params.drive_mode));
    }
    if (app->include_self_field_check) {
        app->include_self_field_check->value(params.include_self_field_in_absorbed_power);
    }
    if (app->field_enabled_check) app->field_enabled_check->value(params.field_enabled);
    if (app->plots_check) app->plots_check->value(params.show_plots);
    if (app->plot_log_check) app->plot_log_check->value(params.plot_log_scale);
    if (app->boundary_choice) app->boundary_choice->value(params.boundary_mode);
    if (app->plot_choice) app->plot_choice->value(params.plot_mode);
    if (app->polarization_choice) app->polarization_choice->value(params.polarization);
    if (app->ion_density_stop_choice) app->ion_density_stop_choice->value(params.ion_density_stop_mode);
    refresh_view_controls(app);
}

void refresh_view_controls(App* app) {
    if (!app || !app->view) {
        return;
    }
    auto& view = app->view->view_params();
    if (app->particle_draw_slider) {
        app->particle_draw_slider->value(
            static_cast<double>(view.particle_draw_fraction * 100.0));
    }
    if (app->heatmap_check) {
        app->heatmap_check->value(view.show_charge_heatmap ? 1 : 0);
    }
    if (app->field_overlay_check) {
        app->field_overlay_check->value(view.show_field_overlay ? 1 : 0);
    }
    for (int s = 0; s < kSpeciesCount; ++s) {
        if (app->species_layer_checks[static_cast<std::size_t>(s)]) {
            app->species_layer_checks[static_cast<std::size_t>(s)]->value(
                view.species_layer_visible[static_cast<std::size_t>(s)] ? 1 : 0);
        }
    }
}

bool apply_double_input(App* app, Fl_Input* input, double& target,
                        const char* label, bool require_positive, bool require_nonnegative) {
    double parsed = 0.0;
    if (!parse_double_text(input->value(), parsed)) {
        set_status(app, std::string{"Invalid number for "} + label);
        set_input_value(input, target);
        return false;
    }
    if (require_positive && parsed <= 0.0) {
        set_status(app, std::string{label} + " must be greater than zero");
        set_input_value(input, target);
        return false;
    }
    if (require_nonnegative && parsed < 0.0) {
        set_status(app, std::string{label} + " must be nonnegative");
        set_input_value(input, target);
        return false;
    }
    target = parsed;
    set_input_value(input, target);
    set_status(app, std::string{label} + " updated");
    return true;
}

bool apply_int_input(App* app, Fl_Input* input, int& target,
                     const char* label, bool require_positive) {
    int parsed = 0;
    if (!parse_int_text(input->value(), parsed)) {
        set_status(app, std::string{"Invalid integer for "} + label);
        set_input_value(input, target);
        return false;
    }
    if (require_positive && parsed <= 0) {
        set_status(app, std::string{label} + " must be greater than zero");
        set_input_value(input, target);
        return false;
    }
    target = parsed;
    set_input_value(input, target);
    set_status(app, std::string{label} + " updated");
    return true;
}

void update_button_label(App* app) {
    if (app->view->simulation().params.running) {
        app->start_pause_button->label("Pause");
    } else {
        app->start_pause_button->label("Start");
    }
    app->start_pause_button->redraw();
}

void start_pause_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    auto& sim = app->view->simulation();
    sim.params.running = !sim.params.running;
    update_button_label(app);
}

void reset_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    app->view->simulation().reset();
    refresh_inputs(app);
    app->view->redraw();
}

void kick_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    double amount = 0.0;
    if (!parse_double_text(app->kick_input->value(), amount) || amount < 0.0) {
        set_status(app, "Thermal kick must be a nonnegative number");
        set_input_value(app->kick_input, 20.0);
        return;
    }
    app->view->simulation().kick_electrons(amount);
    set_status(app, "Thermal kick applied");
    app->view->redraw();
}

void export_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    std::string error;
    auto& sim = app->view->simulation();
    const std::string html_path = "plasma_statistics.html";
    const std::string csv_path = "plasma_particle_statistics.csv";
    if (sim.export_statistics_page(html_path, csv_path, error)) {
        set_status(app, std::string{"Exported "} + html_path + " and " + csv_path);
    } else {
        set_status(app, error);
    }
    app->view->redraw();
}

void seed_count_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_int_input(app, input, sim.plasma_params.seed_particle_count, "seed count", true)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void bounce_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.boundary_bounce, "boundary bounce", false, true)) {
        app->view->redraw();
    }
}

void field_phase_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.field_phase, "field phase", false, false)) {
        app->view->redraw();
    }
}

void field_angle_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.field_angle, "field angle", false, false)) {
        app->view->redraw();
    }
}

void field_ellipticity_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.field_ellipticity, "field ellipticity", false, false)) {
        app->view->redraw();
    }
}

void field_wave_number_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.field_wave_number, "field wave number", false, false)) {
        app->view->redraw();
    }
}

void magnetic_bz_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.magnetic_bz, "magnetic Bz", false, false)) {
        app->view->redraw();
    }
}

void dt_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.dt_s, "PIC-MCC dt", true, false)) {
        app->view->redraw();
    }
}

void pressure_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.pressure_pa, "krypton pressure", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void gas_temperature_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.gas_temperature_k, "gas temperature", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void domain_width_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.domain_width_um, "domain width", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void domain_height_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.domain_height_um, "domain height", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void apply_grid_params(App* app) {
    auto& sim = app->view->simulation();
    sim.sanitize_physical_params();
    sim.compute_fields();
    sim.compute_diagnostics();
    refresh_inputs(app);
    app->view->redraw();
}

void grid_cols_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_int_input(app, input, sim.plasma_params.grid_cols, "Poisson grid cols", true)) {
        apply_grid_params(app);
    }
}

void grid_rows_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_int_input(app, input, sim.plasma_params.grid_rows, "Poisson grid rows", true)) {
        apply_grid_params(app);
    }
}

void poisson_iterations_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_int_input(app, input, sim.plasma_params.poisson_iterations, "Poisson SOR iterations", true)) {
        apply_grid_params(app);
    }
}

void poisson_sor_omega_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.poisson_sor_omega,
                           "Poisson SOR omega", true, false)) {
        apply_grid_params(app);
    }
}

void slab_thickness_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.slab_thickness_um, "slab thickness", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void seed_temperature_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.seed_electron_temperature_ev,
                            "seed electron energy", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void superparticle_weight_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.superparticle_weight,
                            "superparticle weight", true, false)) {
        sim.reset();
        refresh_inputs(app);
        app->view->redraw();
    }
}

void microwave_frequency_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.microwave_frequency_hz,
                            "microwave frequency", false, true)) {
        app->view->redraw();
    }
}

void microwave_e0_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.plasma_params.microwave_e0_v_m,
                            "microwave E0", false, true)) {
        app->view->redraw();
    }
}

void hdf5_window_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    apply_double_input(app, input, sim.plasma_params.hdf5_capture_window_s,
                       "HDF5 capture window", true, false);
}

void hdf5_interval_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    apply_double_input(app, input, sim.plasma_params.hdf5_sample_interval_s,
                       "HDF5 sample interval", true, false);
}

void hdf5_export_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    auto& sim = app->view->simulation();

    double window_s = 0.0;
    double interval_s = 0.0;
    if (!parse_double_text(app->hdf5_window_input->value(), window_s) || window_s <= 0.0) {
        set_status(app, "HDF5 capture window must be greater than zero seconds");
        set_input_value(app->hdf5_window_input, sim.plasma_params.hdf5_capture_window_s);
        return;
    }
    if (!parse_double_text(app->hdf5_interval_input->value(), interval_s) || interval_s <= 0.0) {
        set_status(app, "HDF5 sample interval must be greater than zero seconds");
        set_input_value(app->hdf5_interval_input, sim.plasma_params.hdf5_sample_interval_s);
        return;
    }

    sim.plasma_params.hdf5_capture_window_s = window_s;
    sim.plasma_params.hdf5_sample_interval_s = interval_s;
    set_input_value(app->hdf5_window_input, window_s);
    set_input_value(app->hdf5_interval_input, interval_s);

    // Build a sensible default name: plasma_<UTC>.h5 in cwd.
    auto utc_default_name = []() {
        std::time_t t = std::time(nullptr);
        std::tm tm{};
        gmtime_r(&t, &tm);
        char buf[64];
        std::strftime(buf, sizeof(buf), "plasma_%Y%m%dT%H%M%SZ.h5", &tm);
        return std::string{buf};
    };

    // Save-file picker. ARC-free FLTK widget on the stack — no `new`/`delete`.
    Fl_Native_File_Chooser chooser;
    chooser.title("Export plasma time-shots to HDF5");
    chooser.type(Fl_Native_File_Chooser::BROWSE_SAVE_FILE);
    chooser.options(Fl_Native_File_Chooser::SAVEAS_CONFIRM |
                    Fl_Native_File_Chooser::USE_FILTER_EXT);
    chooser.filter("HDF5\t*.h5");
    chooser.preset_file(utc_default_name().c_str());
    const int result = chooser.show();
    if (result != 0) {
        // -1 = error, 1 = cancel
        if (result < 0 && chooser.errmsg()) {
            set_status(app, std::string{"HDF5 export cancelled: "} + chooser.errmsg());
        } else {
            set_status(app, "HDF5 export cancelled");
        }
        return;
    }
    const std::string output_path = chooser.filename() ? chooser.filename() : utc_default_name();

    const bool was_running = sim.params.running;
    sim.params.running = false;
    update_button_label(app);

    std::string error;
    set_status(app, std::string{"Recording HDF5 plasma time-shots to "} + output_path + "...");
    set_hdf5_progress(app, "HDF5 export starting");
    set_hdf5_progress_value(app, 0.0);

    const bool ok = sim.export_hdf5_timeshots(
        output_path, window_s, interval_s, error,
        [&](const Hdf5Progress& progress) {
            const double fraction = progress.window_s > 0.0
                ? clamp_value(progress.captured_s / progress.window_s, 0.0, 1.0) : 0.0;
            set_hdf5_progress_value(app, 100.0 * fraction);
            std::ostringstream ss;
            ss << "HDF5 " << std::fixed << std::setprecision(1) << (100.0 * fraction)
               << "%   sim " << std::scientific << std::setprecision(3)
               << progress.captured_s << " / " << progress.window_s << " s"
               << "\nsteps " << progress.steps_done << " / " << progress.estimated_total_steps
               << "   samples " << progress.samples_written
               << "   elapsed " << format_duration(progress.elapsed_wall_s)
               << "   ETA " << format_duration(progress.eta_wall_s);
            set_hdf5_progress(app, ss.str());
            app->view->redraw();
            Fl::check();
        });

    sim.params.running = was_running;
    update_button_label(app);

    if (ok) {
        set_status(app, std::string{"Exported "} + output_path);
        set_hdf5_progress(app, std::string{"HDF5 export complete: "} + output_path);
        set_hdf5_progress_value(app, 100.0);
    } else {
        set_status(app, error);
        set_hdf5_progress(app, "HDF5 export failed");
    }
    app->view->redraw();
}

void plots_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->simulation().params.show_plots = check->value();
    set_status(app, check->value() ? "Plots enabled" : "Plots hidden");
    app->view->redraw();
}

void plot_log_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->simulation().params.plot_log_scale = check->value();
    set_status(app, check->value() ? "Plot counts use log scale" : "Plot counts use linear scale");
    app->view->redraw();
}

void plot_choice_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    app->view->simulation().params.plot_mode = choice->value();
    set_status(app, std::string{"Plot mode set to "} + plot_mode_name(choice->value()));
    app->view->redraw();
}

void particle_draw_slider_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* slider = static_cast<Fl_Slider*>(w);
    app->view->view_params().particle_draw_fraction =
        clamp_value(slider->value() / 100.0, 0.0, 1.0);
    app->view->redraw();
}

void heatmap_check_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->view_params().show_charge_heatmap = check->value() != 0;
    app->view->redraw();
}

void field_overlay_check_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->view_params().show_field_overlay = check->value() != 0;
    app->view->redraw();
}

void species_layer_check_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    if (!app || !app->view || !check) {
        return;
    }
    const int species_index = species_layer_index_for_widget(app, w);
    if (species_index < 0 || species_index >= kSpeciesCount) {
        return;
    }
    app->view->view_params().species_layer_visible[static_cast<std::size_t>(species_index)] =
        check->value() != 0;
    app->view->redraw();
    refresh_species_panel_if_visible(app);
}

void species_layers_all_cb(Fl_Widget* w, void* data) {
    (void)w;
    App* app = static_cast<App*>(data);
    app->view->view_params().species_layer_visible.fill(true);
    refresh_view_controls(app);
    app->view->redraw();
    refresh_species_panel_if_visible(app);
    set_status(app, "All species layers visible");
}

void species_layers_none_cb(Fl_Widget* w, void* data) {
    (void)w;
    App* app = static_cast<App*>(data);
    app->view->view_params().species_layer_visible.fill(false);
    refresh_view_controls(app);
    app->view->redraw();
    refresh_species_panel_if_visible(app);
    set_status(app, "All species layers hidden");
}

void species_panel_button_cb(Fl_Widget* w, void* data) {
    (void)w;
    App* app = static_cast<App*>(data);
    if (!app->species_panel) {
        return;
    }
    app->species_panel->toggle();
    const bool open = app->species_panel->visible();
    app->view->set_species_panel_open(open);
    if (open) {
        app->species_panel->update_from(
            app->view->simulation(),
            app->view->view_params(),
            app->view->last_drawn_particles(),
            app->view->last_total_particles());
        set_status(app, "Species inventory window opened");
    } else {
        set_status(app, "Species inventory window closed");
    }
    app->view->redraw();
}

void boundary_choice_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    auto& sim = app->view->simulation();
    sim.params.boundary_mode = choice->value();
    sim.apply_boundaries_to_all_particles();
    sim.grid.invalidate_poisson_solver_state();
    sim.compute_fields();
    sim.compute_diagnostics();
    set_status(app, std::string{"Boundary mode set to "} + boundary_mode_name(choice->value()));
    app->view->redraw();
}

void ion_density_stop_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    app->view->simulation().params.ion_density_stop_mode = choice->value();
    set_status(app, std::string{"Ion density stop set to "} + ion_density_stop_name(choice->value()));
    app->view->redraw();
}

void drive_mode_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    auto& sim = app->view->simulation();
    sim.params.drive_mode = static_cast<ElectricDriveMode>(choice->value());
    sanitize_drive_params(sim.params, sim.plasma_params);
    refresh_inputs(app);
    set_status(app, std::string{"Drive mode: "} + drive_mode_name(choice->value()));
    app->view->redraw();
}

void include_self_field_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->simulation().params.include_self_field_in_absorbed_power = check->value() != 0;
    set_status(app, check->value() ? "Self-field absorbed power on" : "Self-field absorbed power off");
    app->view->redraw();
}

void beam_waist_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.beam_waist_m, "beam waist", true, false)) {
        app->view->redraw();
    }
}

void beam_center_x_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.beam_center_x_m, "beam center x", false, false)) {
        app->view->redraw();
    }
}

void beam_center_y_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.beam_center_y_m, "beam center y", false, false)) {
        app->view->redraw();
    }
}

void ebeam_power_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.ebeam_power_w, "e-beam power", false, false)) {
        app->view->redraw();
    }
}

void ebeam_radius_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* input = static_cast<Fl_Input*>(w);
    auto& sim = app->view->simulation();
    if (apply_double_input(app, input, sim.params.ebeam_radius_m, "e-beam radius", true, false)) {
        app->view->redraw();
    }
}

void field_enabled_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* check = static_cast<Fl_Check_Button*>(w);
    app->view->simulation().params.field_enabled = check->value();
    set_status(app, check->value() ? "Microwave field enabled" : "Microwave field disabled");
    app->view->redraw();
}

void polarization_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    app->view->simulation().params.polarization = choice->value();
    set_status(app, std::string{"Polarization set to "} + polarization_name(choice->value()));
    app->view->redraw();
}

void backend_choice_cb(Fl_Widget* w, void* data) {
    App* app = static_cast<App*>(data);
    auto* choice = static_cast<Fl_Choice*>(w);
    const BackendKind kind = (choice->value() == 1) ? BackendKind::Metal : BackendKind::Cpu;
    if (!backend_available(kind)) {
        set_status(app, std::string{"Backend "} + backend_kind_name(kind) + " unavailable on this machine");
        choice->value(0);
        return;
    }
    app->view->simulation().set_backend(kind);
    set_status(app, std::string{"Backend switched to "} + app->view->simulation().backend_name());
    app->view->redraw();
}

void bench_run_cb(Fl_Widget*, void* data) {
    App* app = static_cast<App*>(data);
    auto& sim = app->view->simulation();
    const bool was_running = sim.params.running;
    sim.params.running = false;
    set_status(app, "Running benchmark (this may take a while)...");
    Fl::check();

    std::vector<bench::Preset> presets;
    const int preset_idx = app->bench_preset_choice ? app->bench_preset_choice->value() : 0;
    if (preset_idx < 0 || preset_idx >= static_cast<int>(bench::all_presets.size())) {
        presets.push_back(bench::all_presets[0]);
    } else {
        presets.push_back(bench::all_presets[preset_idx]);
    }

    std::vector<BackendKind> backends = {BackendKind::Cpu};
    if (backend_available(BackendKind::Metal)) backends.push_back(BackendKind::Metal);

    auto out = bench::run_suite(backends, presets);

    std::ostringstream ss;
    ss << "Benchmark complete. Wrote " << out.csv_path << " and " << out.html_path;
    for (const auto& r : out.rows) {
        ss << "\n  " << r.preset << " " << r.backend
           << ": " << std::fixed << std::setprecision(1) << r.wall_ms << " ms wall, "
           << std::scientific << std::setprecision(2) << r.particle_steps_per_s << " p-steps/s";
    }
    set_status(app, ss.str());

    sim.params.running = was_running;
    sim.set_backend(sim.backend_kind());
    app->view->redraw();
}

Fl_Input* make_input(int x, int y, int w, int h, const char* label, const std::string& initial) {
    auto* input = new Fl_Input{x, y, w, h, label};
    input->align(FL_ALIGN_TOP_LEFT);
    input->value(initial.c_str());
    input->when(FL_WHEN_ENTER_KEY_ALWAYS);
    return input;
}

void timer_cb(void* data) {
    App* app = static_cast<App*>(data);
    auto& sim = app->view->simulation();
    if (sim.params.running) {
        constexpr int substeps = 3;
        for (int i = 0; i < substeps; ++i) {
            sim.step();
        }
    }
    app->view->redraw();
    if (app->species_panel && app->species_panel->visible()) {
        app->species_panel->update_from(
            sim,
            app->view->view_params(),
            app->view->last_drawn_particles(),
            app->view->last_total_particles());
    }
    Fl::repeat_timeout(1.0 / 60.0, timer_cb, data);
}

}  // namespace

int build_app(App& app, int window_w, int window_h, int panel_w, int argc, char** argv) {
    app.panel_width = panel_w;
    app.window = std::make_unique<Fl_Window>(window_w, window_h,
        "FLTK + OpenGL Krypton Plasma PIC-MCC Demo");
    app.window->begin();

    auto* layout = new SplitLayout{0, 0, window_w, window_h, app};
    app.layout = layout;
    app.layout->begin();

    const int view_w = window_w - panel_w;
    app.view = new View{0, 0, view_w, window_h};

    app.controls = new Fl_Scroll{view_w, 0, panel_w, window_h};
    app.controls->type(Fl_Scroll::VERTICAL_ALWAYS);
    app.controls->box(FL_FLAT_BOX);
    app.controls->color(FL_BACKGROUND_COLOR);
    app.controls->begin();

    // FLTK widget coordinates are in the parent window's coordinate space, even
    // when widgets are clipped and scrolled by Fl_Scroll.
    const int px = view_w + 24;
    int py = 32;
    const int sw = panel_w - 56;
    const int sh = 24;
    const int gap = 48;

    auto* title = new Fl_Box{px, py - 12, sw, 30, "PIC-MCC Controls"};
    title->labelfont(FL_BOLD);
    title->labelsize(16);
    title->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    py += 44;

    app.start_pause_button = new Fl_Button{px, py, 72, 30, "Pause"};
    app.reset_button = new Fl_Button{px + 82, py, 72, 30, "Reset"};
    app.kick_button = new Fl_Button{px + 164, py, 58, 30, "Kick"};
    app.export_button = new Fl_Button{px + 232, py, 72, 30, "Export"};
    app.start_pause_button->callback(start_pause_cb, &app);
    app.reset_button->callback(reset_cb, &app);
    app.kick_button->callback(kick_cb, &app);
    app.export_button->callback(export_cb, &app);
    py += 54;

    auto& params = app.view->simulation().params;
    auto& plasma = app.view->simulation().plasma_params;

    auto add_section = [&](const char* text) {
        auto* box = new Fl_Box{px, py, sw, 22, text};
        box->labelfont(FL_BOLD);
        box->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
        py += 42;
    };

    auto add_input = [&](Fl_Input*& slot, const char* label,
                          const std::string& value, Fl_Callback* cb) {
        slot = make_input(px, py, sw, sh, label, value);
        slot->callback(cb, &app);
        py += gap;
    };

    add_section("Core model");
    add_input(app.seed_count_input, "seed particle count",
              std::to_string(plasma.seed_particle_count), seed_count_cb);
    add_input(app.bounce_input, "boundary bounce (>= 0)",
              format_double(params.boundary_bounce, 10), bounce_cb);

    auto* boundary_label = new Fl_Box{px, py - 18, sw, 16, "boundary mode"};
    boundary_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.boundary_choice = new Fl_Choice{px, py, sw, sh};
    app.boundary_choice->add("static reflective");
    app.boundary_choice->add("torus wrapped");
    app.boundary_choice->value(params.boundary_mode);
    app.boundary_choice->callback(boundary_choice_cb, &app);
    py += gap;

    app.kick_input = make_input(px, py, sw, sh, "kick amount eV (>= 0)", "20");
    py += gap;

    add_section("View");
    app.plots_check = new Fl_Check_Button{px, py, sw, 28, "show plot overlay"};
    app.plots_check->callback(plots_cb, &app);
    py += 42;

    auto* plot_label = new Fl_Box{px, py - 18, sw, 16, "plot mode"};
    plot_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.plot_choice = new Fl_Choice{px, py, sw, sh};
    app.plot_choice->add("overview");
    app.plot_choice->add("electron energy");
    app.plot_choice->add("ion density");
    app.plot_choice->add("ionization rate");
    app.plot_choice->add("charge field");
    app.plot_choice->add("absorbed power");
    app.plot_choice->add("species populations");
    app.plot_choice->value(params.plot_mode);
    app.plot_choice->callback(plot_choice_cb, &app);
    py += gap;

    app.plot_log_check = new Fl_Check_Button{px, py, sw, 28, "log-scale histogram counts"};
    app.plot_log_check->callback(plot_log_cb, &app);
    py += gap;

    auto* draw_label = new Fl_Box{px, py - 18, sw, 16, "viewport draw % (performance)"};
    draw_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.particle_draw_slider = new Fl_Slider{px, py, sw, sh, nullptr};
    app.particle_draw_slider->type(FL_HORIZONTAL);
    app.particle_draw_slider->bounds(0.0, 100.0);
    app.particle_draw_slider->value(100.0);
    app.particle_draw_slider->step(1.0);
    app.particle_draw_slider->callback(particle_draw_slider_cb, &app);
    py += gap;

    app.heatmap_check = new Fl_Check_Button{px, py, sw, 28, "charge heatmap layer"};
    app.heatmap_check->value(1);
    app.heatmap_check->callback(heatmap_check_cb, &app);
    py += 42;

    app.field_overlay_check = new Fl_Check_Button{px, py, sw, 28, "E-field overlay layer"};
    app.field_overlay_check->value(1);
    app.field_overlay_check->callback(field_overlay_check_cb, &app);
    py += 42;

    auto* species_label = new Fl_Box{px, py - 18, sw, 16, "particle species layers"};
    species_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    for (int s = 0; s < kSpeciesCount; ++s) {
        const auto species = static_cast<Species>(s);
        std::string label = std::string{"layer "} + species_symbol(species);
        app.species_layer_checks[static_cast<std::size_t>(s)] =
            new Fl_Check_Button{px, py, sw, 26};
        app.species_layer_checks[static_cast<std::size_t>(s)]->copy_label(label.c_str());
        app.species_layer_checks[static_cast<std::size_t>(s)]->value(1);
        app.species_layer_checks[static_cast<std::size_t>(s)]->callback(
            species_layer_check_cb,
            &app);
        py += 30;
    }

    app.species_layers_all_button = new Fl_Button{px, py, 78, 28, "Show all"};
    app.species_layers_none_button = new Fl_Button{px + 86, py, 78, 28, "Hide all"};
    app.species_layers_all_button->callback(species_layers_all_cb, &app);
    app.species_layers_none_button->callback(species_layers_none_cb, &app);
    py += 42;

    app.species_panel_button = new Fl_Button{px, py, sw, 30, "Species counts..."};
    app.species_panel_button->callback(species_panel_button_cb, &app);
    py += 48;

    add_section("Krypton plasma");
    add_input(app.dt_input, "PIC-MCC dt (s > 0)", format_double(plasma.dt_s, 10), dt_cb);
    add_input(app.pressure_input, "Kr pressure (Pa > 0)",
              format_double(plasma.pressure_pa, 10), pressure_cb);
    add_input(app.gas_temperature_input, "gas temperature (K > 0)",
              format_double(plasma.gas_temperature_k, 10), gas_temperature_cb);
    add_input(app.domain_width_input, "domain width (um > 0)",
              format_double(plasma.domain_width_um, 10), domain_width_cb);
    add_input(app.domain_height_input, "domain height (um > 0)",
              format_double(plasma.domain_height_um, 10), domain_height_cb);
    add_input(app.slab_thickness_input, "slab thickness (um > 0)",
              format_double(plasma.slab_thickness_um, 10), slab_thickness_cb);
    add_input(app.seed_temperature_input, "seed electron mean energy (eV)",
              format_double(plasma.seed_electron_temperature_ev, 10), seed_temperature_cb);
    add_input(app.superparticle_weight_input, "superparticle weight (> 0)",
              format_double(plasma.superparticle_weight, 10), superparticle_weight_cb);

    auto* ion_stop_label = new Fl_Box{px, py - 18, sw, 16, "ion density stop"};
    ion_stop_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.ion_density_stop_choice = new Fl_Choice{px, py, sw, sh};
    app.ion_density_stop_choice->add("off");
    app.ion_density_stop_choice->add("1e12 cm^-3");
    app.ion_density_stop_choice->add("1e13 cm^-3");
    app.ion_density_stop_choice->add("1e14 cm^-3");
    app.ion_density_stop_choice->add("1e15 cm^-3");
    app.ion_density_stop_choice->value(params.ion_density_stop_mode);
    app.ion_density_stop_choice->callback(ion_density_stop_cb, &app);
    py += gap;

    add_section("PIC grid");
    add_input(app.grid_cols_input, "Poisson grid cols (>= 3)",
              std::to_string(plasma.grid_cols), grid_cols_cb);
    add_input(app.grid_rows_input, "Poisson grid rows (>= 3)",
              std::to_string(plasma.grid_rows), grid_rows_cb);
    add_input(app.poisson_iterations_input, "Poisson SOR iterations (>= 1)",
              std::to_string(plasma.poisson_iterations), poisson_iterations_cb);
    add_input(app.poisson_sor_omega_input, "Poisson SOR omega (1-1.95)",
              format_double(plasma.poisson_sor_omega, 10), poisson_sor_omega_cb);

    add_section("HDF5 export");
    add_input(app.hdf5_window_input, "capture window (s > 0)",
              format_double(plasma.hdf5_capture_window_s, 10), hdf5_window_cb);
    add_input(app.hdf5_interval_input, "sample interval (s > 0)",
              format_double(plasma.hdf5_sample_interval_s, 10), hdf5_interval_cb);

    app.hdf5_export_button = new Fl_Button{px, py, sw, 30, "Export HDF5"};
    app.hdf5_export_button->callback(hdf5_export_cb, &app);
    py += 42;

    app.hdf5_progress = new Fl_Progress{px, py, sw, 18};
    app.hdf5_progress->minimum(0.0);
    app.hdf5_progress->maximum(100.0);
    app.hdf5_progress->value(0.0);
    app.hdf5_progress->color(FL_BACKGROUND2_COLOR);
    app.hdf5_progress->selection_color(FL_BLUE);
    py += 28;

    app.hdf5_progress_box = new Fl_Box{px, py, sw, 58, "HDF5 export idle"};
    app.hdf5_progress_box->align(FL_ALIGN_LEFT | FL_ALIGN_TOP | FL_ALIGN_INSIDE);
    app.hdf5_progress_box->labelsize(12);
    py += 76;

    add_section("Electric / magnetic field");
    auto* drive_label = new Fl_Box{px, py - 18, sw, 16, "electric drive mode"};
    drive_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.drive_mode_choice = new Fl_Choice{px, py, sw, sh};
    app.drive_mode_choice->add("off");
    app.drive_mode_choice->add("self field only");
    app.drive_mode_choice->add("plane wave");
    app.drive_mode_choice->add("uniform AC");
    app.drive_mode_choice->add("gaussian beam");
    app.drive_mode_choice->add("electron beam");
    app.drive_mode_choice->value(static_cast<int>(params.drive_mode));
    app.drive_mode_choice->callback(drive_mode_cb, &app);
    py += gap;

    app.include_self_field_check =
        new Fl_Check_Button{px, py, sw, 28, "include self-field in absorbed power"};
    app.include_self_field_check->value(params.include_self_field_in_absorbed_power);
    app.include_self_field_check->callback(include_self_field_cb, &app);
    py += 44;

    app.field_enabled_check = new Fl_Check_Button{px, py, sw, 28, "enable microwave field (legacy)"};
    app.field_enabled_check->callback(field_enabled_cb, &app);
    py += 44;

    auto* choice_label = new Fl_Box{px, py - 18, sw, 16, "polarization"};
    choice_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.polarization_choice = new Fl_Choice{px, py, sw, sh};
    app.polarization_choice->add("linear");
    app.polarization_choice->add("circular");
    app.polarization_choice->add("elliptical");
    app.polarization_choice->value(params.polarization);
    app.polarization_choice->callback(polarization_cb, &app);
    py += gap;

    add_input(app.microwave_frequency_input, "microwave frequency (Hz)",
              format_double(plasma.microwave_frequency_hz, 10), microwave_frequency_cb);
    add_input(app.microwave_e0_input, "microwave E0 (V/m)",
              format_double(plasma.microwave_e0_v_m, 10), microwave_e0_cb);
    add_input(app.field_phase_input, "field phase",
              format_double(params.field_phase, 10), field_phase_cb);
    add_input(app.field_angle_input, "field major-axis angle",
              format_double(params.field_angle, 10), field_angle_cb);
    add_input(app.field_ellipticity_input, "ellipticity ratio",
              format_double(params.field_ellipticity, 10), field_ellipticity_cb);
    add_input(app.field_wave_number_input, "wave number",
              format_double(params.field_wave_number, 10), field_wave_number_cb);
    add_input(app.magnetic_bz_input, "magnetic Bz (Higuera-Cary push)",
              format_double(params.magnetic_bz, 10), magnetic_bz_cb);
    add_input(app.beam_waist_input, "beam waist (m)",
              format_double(params.beam_waist_m, 10), beam_waist_cb);
    add_input(app.beam_center_x_input, "beam center x (m)",
              format_double(params.beam_center_x_m, 10), beam_center_x_cb);
    add_input(app.beam_center_y_input, "beam center y (m)",
              format_double(params.beam_center_y_m, 10), beam_center_y_cb);
    add_input(app.ebeam_power_input, "e-beam power (W)",
              format_double(params.ebeam_power_w, 10), ebeam_power_cb);
    add_input(app.ebeam_radius_input, "e-beam radius (m)",
              format_double(params.ebeam_radius_m, 10), ebeam_radius_cb);

    py += 4;
    add_section("Backend & benchmark");
    auto* backend_label = new Fl_Box{px, py - 18, sw, 16, "compute backend"};
    backend_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.backend_choice = new Fl_Choice{px, py, sw, sh};
    app.backend_choice->add("CPU");
    app.backend_choice->add("Metal");
    app.backend_choice->value(app.view->simulation().backend_kind() == BackendKind::Metal ? 1 : 0);
    if (!backend_available(BackendKind::Metal)) {
        // FLTK: deactivate() is the API; widget still owned by parent group.
        app.backend_choice->deactivate();
    }
    app.backend_choice->callback(backend_choice_cb, &app);
    py += gap;

    auto* bench_label = new Fl_Box{px, py - 18, sw, 16, "benchmark preset"};
    bench_label->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    app.bench_preset_choice = new Fl_Choice{px, py, sw - 100, sh};
    for (const auto& p : bench::all_presets) app.bench_preset_choice->add(p.name);
    app.bench_preset_choice->value(0);
    app.bench_run_button = new Fl_Button{px + sw - 96, py, 96, sh, "Run bench"};
    app.bench_run_button->callback(bench_run_cb, &app);
    py += gap;

    py += 8;
    app.status_box = new Fl_Box{px, py, sw, 58,
        "Enter edits with Return. Export writes HTML and CSV."};
    app.status_box->align(FL_ALIGN_LEFT | FL_ALIGN_TOP | FL_ALIGN_INSIDE);
    app.status_box->labelsize(12);
    py += 78;

    // Spacer marks the bottom of the scrollable content.
    new Fl_Box{px, py, sw, 1, ""};
    app.controls->end();
    app.controls->init_sizes();
    app.controls->scroll_to(0, 0);

    app.layout->end();
    app.window->end();

    // Do not set resizable to View: FLTK would stretch the GL widget over the
    // full window and hide the control panel.
    app.window->resizable(app.layout);
    layout->apply_layout();

    // Construct after main window children exist: SpeciesPanel creates a
    // top-level Fl_Window and must not become Fl_Group::current() before View.
    app.species_panel = std::make_unique<SpeciesPanel>();

    app.window->show(argc, argv);
    app.view->valid(0);
    app.view->redraw();

    app.view->simulation().compute_diagnostics();
    refresh_inputs(&app);
    update_button_label(&app);

    Fl::add_timeout(1.0 / 60.0, timer_cb, &app);
    return Fl::run();
}

}  // namespace demoexcimer
