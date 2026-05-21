#include "demoexcimer/core/params.h"

#include <cstring>

namespace demoexcimer {

const char* electric_drive_mode_name(ElectricDriveMode mode) {
    switch (mode) {
        case ElectricDriveMode::Off: return "off";
        case ElectricDriveMode::SelfFieldOnly: return "self_field_only";
        case ElectricDriveMode::PlaneWave: return "plane_wave";
        case ElectricDriveMode::UniformAC: return "uniform_ac";
        case ElectricDriveMode::GaussianBeam: return "gaussian_beam";
        case ElectricDriveMode::ElectronBeamDeposition: return "electron_beam";
        default: return "unknown";
    }
}

const char* magnetic_field_kind_name(MagneticFieldKind kind) {
    switch (kind) {
        case MagneticFieldKind::Uniform: return "uniform";
        case MagneticFieldKind::GridPrescribed: return "grid";
        default: return "unknown";
    }
}

void sanitize_drive_params(SimParams& params, PlasmaParams& plasma) {
    if (params.drive_mode == ElectricDriveMode::UniformAC) {
        params.field_wave_number = 0.0;
        params.field_enabled = true;
    }
    if (params.drive_mode == ElectricDriveMode::PlaneWave && params.field_enabled) {
        // Legacy toggle.
    } else if (params.drive_mode != ElectricDriveMode::Off &&
               params.drive_mode != ElectricDriveMode::SelfFieldOnly &&
               params.drive_mode != ElectricDriveMode::ElectronBeamDeposition) {
        params.field_enabled = true;
    }
    if (params.drive_mode == ElectricDriveMode::Off) {
        params.field_enabled = false;
    }
    if (params.drive_mode == ElectricDriveMode::SelfFieldOnly) {
        params.field_enabled = false;
    }
    if (params.beam_waist_m <= 0.0) {
        params.beam_waist_m = 1.0e-6;
    }
    if (params.ebeam_radius_m <= 0.0) {
        params.ebeam_radius_m = 1.0e-6;
    }
    if (params.electrode_right_col < 0) {
        params.electrode_right_col = plasma.grid_cols - 1;
    }
    (void)plasma;
}

void apply_drive_preset(SimParams& params, PlasmaParams& plasma, const char* preset_name) {
    if (!preset_name) {
        return;
    }
    if (std::strcmp(preset_name, "uniform_ac") == 0 || std::strcmp(preset_name, "ecr_precursor") == 0) {
        params.drive_mode = ElectricDriveMode::UniformAC;
        params.field_enabled = true;
        params.field_wave_number = 0.0;
        params.magnetic_bz = 0.1;
        plasma.microwave_frequency_hz = 2.45e9;
        sanitize_drive_params(params, plasma);
        return;
    }
    if (std::strcmp(preset_name, "discharge_krf") == 0) {
        params.drive_mode = ElectricDriveMode::SelfFieldOnly;
        params.field_enabled = false;
        params.include_self_field_in_absorbed_power = true;
        params.electrode_bc_enabled = true;
        params.electrode_left_phi_v = 0.0;
        params.electrode_right_phi_v = 500.0;
        sanitize_drive_params(params, plasma);
        return;
    }
    if (std::strcmp(preset_name, "ebeam_krf") == 0) {
        params.drive_mode = ElectricDriveMode::ElectronBeamDeposition;
        params.field_enabled = false;
        params.ebeam_power_w = 1.0e5;
        sanitize_drive_params(params, plasma);
        return;
    }
    if (std::strcmp(preset_name, "gaussian_beam") == 0) {
        params.drive_mode = ElectricDriveMode::GaussianBeam;
        params.field_enabled = true;
        params.beam_waist_m = 0.5e-6;
        sanitize_drive_params(params, plasma);
        return;
    }
}

}  // namespace demoexcimer
