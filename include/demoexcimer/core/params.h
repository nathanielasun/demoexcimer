#pragma once

namespace demoexcimer {

enum class ElectricDriveMode : int {
    Off = 0,
    SelfFieldOnly = 1,
    PlaneWave = 2,
    UniformAC = 3,
    GaussianBeam = 4,
    ElectronBeamDeposition = 5,
};

enum class MagneticFieldKind : int {
    Uniform = 0,
    GridPrescribed = 1,
};

struct SimParams {
    bool running = true;
    bool show_plots = true;
    int plot_mode = 0;
    bool plot_log_scale = false;
    int ion_density_stop_mode = 0;

    int boundary_mode = 0;
    double boundary_bounce = 0.85;

    // Legacy microwave toggle; when true and drive_mode is PlaneWave, drive is on.
    bool field_enabled = false;
    ElectricDriveMode drive_mode = ElectricDriveMode::Off;
    int polarization = 0;
    double field_phase = 0.0;
    double field_angle = 0.0;
    double field_ellipticity = 0.5;
    double field_wave_number = 0.0;

    bool include_self_field_in_absorbed_power = false;

    double beam_center_x_m = 0.0;
    double beam_center_y_m = 0.0;
    double beam_waist_m = 1.0e-6;

    double ebeam_power_w = 0.0;
    double ebeam_radius_m = 1.0e-6;

    MagneticFieldKind magnetic_kind = MagneticFieldKind::Uniform;
    double magnetic_bz = 0.0;
    double magnetic_bx = 0.0;
    double magnetic_by = 0.0;

    bool electrode_bc_enabled = false;
    double electrode_left_phi_v = 0.0;
    double electrode_right_phi_v = 0.0;
    int electrode_left_col = 0;
    int electrode_right_col = -1;
};

struct PlasmaParams {
    int seed_particle_count = 1024;

    double dt_s = 2.0e-13;
    double domain_width_um = 1.0;
    double domain_height_um = 1.0;
    double slab_thickness_um = 1.0;

    double pressure_pa = 101325.0;
    double gas_temperature_k = 300.0;
    double seed_electron_temperature_ev = 2.5;

    double seed_ion_density_cm3 = 1.0e13;
    double superparticle_weight = 1.0;

    double kr_mole_fraction = 1.0;
    double f2_mole_fraction = 0.0;

    double microwave_frequency_hz = 2.45e9;
    double microwave_e0_v_m = 2.5e6;

    bool state_network_enabled = false;
    int state_ode_substeps = 1;
    double kr_pooling_rate_m6_s = 0.0;
    double krf_quench_rate_m3_s = 0.0;
    double stimulated_emission_coeff = 0.0;

    int grid_cols = 33;
    int grid_rows = 33;
    int poisson_iterations = 80;
    double poisson_sor_omega = 1.72;

    double hdf5_capture_window_s = 5.0e-12;
    double hdf5_sample_interval_s = 5.0e-14;

    bool metal_gpu_mcc = false;
};

const char* electric_drive_mode_name(ElectricDriveMode mode);
const char* magnetic_field_kind_name(MagneticFieldKind kind);
void apply_drive_preset(SimParams& params, PlasmaParams& plasma, const char* preset_name);
void sanitize_drive_params(SimParams& params, PlasmaParams& plasma);

}  // namespace demoexcimer
