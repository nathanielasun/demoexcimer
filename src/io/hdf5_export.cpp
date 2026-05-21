#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include <hdf5.h>

#include "demoexcimer/diag/diagnostics.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/ui/labels.h"
#include "demoexcimer/simulation.h"

namespace demoexcimer {

namespace {

bool write_double_dataset(hid_t group, const char* name,
                          const std::vector<double>& values, std::string& error) {
    const hsize_t dims[1] = {static_cast<hsize_t>(values.size())};
    hid_t space = H5Screate_simple(1, dims, nullptr);
    if (space < 0) {
        error = std::string{"could not create HDF5 dataspace for "} + name;
        return false;
    }
    hid_t dataset = H5Dcreate2(group, name, H5T_NATIVE_DOUBLE, space,
                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dataset < 0) {
        H5Sclose(space);
        error = std::string{"could not create HDF5 dataset "} + name;
        return false;
    }
    const herr_t status = H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                                   H5P_DEFAULT, values.data());
    H5Dclose(dataset);
    H5Sclose(space);
    if (status < 0) {
        error = std::string{"could not write HDF5 dataset "} + name;
        return false;
    }
    return true;
}

bool write_scalar_attr(hid_t object, const char* name, hid_t type,
                       const void* value, std::string& error) {
    hid_t space = H5Screate(H5S_SCALAR);
    if (space < 0) {
        error = std::string{"could not create HDF5 attribute dataspace for "} + name;
        return false;
    }
    hid_t attr = H5Acreate2(object, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0) {
        H5Sclose(space);
        error = std::string{"could not create HDF5 attribute "} + name;
        return false;
    }
    const herr_t status = H5Awrite(attr, type, value);
    H5Aclose(attr);
    H5Sclose(space);
    if (status < 0) {
        error = std::string{"could not write HDF5 attribute "} + name;
        return false;
    }
    return true;
}

bool write_double_attr(hid_t object, const char* name, double value, std::string& error) {
    return write_scalar_attr(object, name, H5T_NATIVE_DOUBLE, &value, error);
}

bool write_int_attr(hid_t object, const char* name, int value, std::string& error) {
    return write_scalar_attr(object, name, H5T_NATIVE_INT, &value, error);
}

bool write_llong_attr(hid_t object, const char* name, long long value, std::string& error) {
    return write_scalar_attr(object, name, H5T_NATIVE_LLONG, &value, error);
}

bool write_string_attr(hid_t object, const char* name, const std::string& value,
                       std::string& error) {
    hid_t type = H5Tcopy(H5T_C_S1);
    if (type < 0) {
        error = std::string{"could not create HDF5 string type for attribute "} + name;
        return false;
    }
    H5Tset_size(type, std::max<std::size_t>(1, value.size() + 1));
    H5Tset_strpad(type, H5T_STR_NULLTERM);

    hid_t space = H5Screate(H5S_SCALAR);
    if (space < 0) {
        H5Tclose(type);
        error = std::string{"could not create HDF5 string attribute dataspace for "} + name;
        return false;
    }
    hid_t attr = H5Acreate2(object, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0) {
        H5Sclose(space);
        H5Tclose(type);
        error = std::string{"could not create HDF5 string attribute "} + name;
        return false;
    }
    const herr_t status = H5Awrite(attr, type, value.c_str());
    H5Aclose(attr);
    H5Sclose(space);
    H5Tclose(type);
    if (status < 0) {
        error = std::string{"could not write HDF5 string attribute "} + name;
        return false;
    }
    return true;
}

bool write_config(hid_t config_group, const SimParams& params,
                  const PlasmaParams& plasma_params, double neutral_density_m3,
                  std::string& error) {
    bool ok = true;
    ok = ok && write_double_attr(config_group, "domain_width_um", plasma_params.domain_width_um, error);
    ok = ok && write_double_attr(config_group, "domain_height_um", plasma_params.domain_height_um, error);
    ok = ok && write_double_attr(config_group, "slab_thickness_um", plasma_params.slab_thickness_um, error);
    ok = ok && write_double_attr(config_group, "dt_s", plasma_params.dt_s, error);
    ok = ok && write_double_attr(config_group, "pressure_pa", plasma_params.pressure_pa, error);
    ok = ok && write_double_attr(config_group, "gas_temperature_k", plasma_params.gas_temperature_k, error);
    ok = ok && write_double_attr(config_group, "neutral_density_m3", neutral_density_m3, error);
    ok = ok && write_double_attr(config_group, "seed_electron_temperature_ev",
                                 plasma_params.seed_electron_temperature_ev, error);
    ok = ok && write_double_attr(config_group, "superparticle_weight",
                                 plasma_params.superparticle_weight, error);
    ok = ok && write_double_attr(config_group, "microwave_frequency_hz",
                                 plasma_params.microwave_frequency_hz, error);
    ok = ok && write_double_attr(config_group, "microwave_e0_v_m",
                                 plasma_params.microwave_e0_v_m, error);
    ok = ok && write_string_attr(config_group, "polarization",
                                 polarization_name(params.polarization), error);
    ok = ok && write_string_attr(config_group, "boundary_mode",
                                 boundary_mode_name(params.boundary_mode), error);
    ok = ok && write_double_attr(config_group, "magnetic_bz_t", params.magnetic_bz, error);
    ok = ok && write_string_attr(config_group, "drive_mode",
                                 electric_drive_mode_name(params.drive_mode), error);
    ok = ok && write_string_attr(config_group, "magnetic_kind",
                                 magnetic_field_kind_name(params.magnetic_kind), error);
    ok = ok && write_int_attr(config_group, "include_self_field_in_absorbed_power",
                              params.include_self_field_in_absorbed_power ? 1 : 0, error);
    ok = ok && write_double_attr(config_group, "beam_waist_m", params.beam_waist_m, error);
    ok = ok && write_double_attr(config_group, "beam_center_x_m", params.beam_center_x_m, error);
    ok = ok && write_double_attr(config_group, "beam_center_y_m", params.beam_center_y_m, error);
    ok = ok && write_double_attr(config_group, "ebeam_power_w", params.ebeam_power_w, error);
    ok = ok && write_double_attr(config_group, "ebeam_radius_m", params.ebeam_radius_m, error);
    ok = ok && write_int_attr(config_group, "poisson_grid_cols", plasma_params.grid_cols, error);
    ok = ok && write_int_attr(config_group, "poisson_grid_rows", plasma_params.grid_rows, error);
    return ok;
}

bool write_hdf5_file(const std::string& hdf5_path,
                     const std::vector<AggregateSnapshot>& snapshots,
                     const SimParams& params, const PlasmaParams& plasma_params,
                     double neutral_density_m3,
                     double capture_start_time_s, double capture_end_time_s,
                     double requested_window_s, double sample_interval_s,
                     std::string& error) {
    hid_t file = H5Fcreate(hdf5_path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) {
        error = "could not create HDF5 file " + hdf5_path;
        return false;
    }

    hid_t plasma_group = -1;
    hid_t timeseries_group = -1;
    hid_t config_group = -1;
    bool ok = true;

    auto fail = [&](const std::string& message) {
        if (ok) {
            error = message;
        }
        ok = false;
    };

    ok = ok && write_string_attr(file, "app_name", "FLTK OpenGL Krypton Plasma PIC-MCC", error);
    ok = ok && write_int_attr(file, "export_version", 1, error);
    ok = ok && write_string_attr(file, "model", "2D3V krypton plasma PIC-MCC", error);
    ok = ok && write_double_attr(file, "capture_start_time_s", capture_start_time_s, error);
    ok = ok && write_double_attr(file, "capture_end_time_s", capture_end_time_s, error);
    ok = ok && write_double_attr(file, "requested_window_s", requested_window_s, error);
    ok = ok && write_double_attr(file, "sample_interval_s", sample_interval_s, error);
    ok = ok && write_llong_attr(file, "actual_sample_count",
                                 static_cast<long long>(snapshots.size()), error);
    ok = ok && write_string_attr(file, "units_note",
        "SI base units except densities in cm^-3 and particle energies in eV where named", error);

    if (ok) {
        plasma_group = H5Gcreate2(file, "plasma", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (plasma_group < 0) fail("could not create HDF5 group /plasma");
    }
    if (ok) {
        timeseries_group = H5Gcreate2(plasma_group, "timeseries",
                                       H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (timeseries_group < 0) fail("could not create HDF5 group /plasma/timeseries");
    }
    if (ok) {
        config_group = H5Gcreate2(plasma_group, "config",
                                   H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (config_group < 0) fail("could not create HDF5 group /plasma/config");
    }
    if (ok) {
        ok = write_config(config_group, params, plasma_params, neutral_density_m3, error);
    }

    auto write_series = [&](const char* name, double AggregateSnapshot::*member) {
        std::vector<double> values;
        values.reserve(snapshots.size());
        for (const auto& snapshot : snapshots) {
            values.push_back(snapshot.*member);
        }
        if (!write_double_dataset(timeseries_group, name, values, error)) {
            ok = false;
        }
    };

    if (ok) {
        write_series("time_s", &AggregateSnapshot::time_s);
        write_series("electron_density_cm3", &AggregateSnapshot::electron_density_cm3);
        write_series("ion_density_cm3", &AggregateSnapshot::ion_density_cm3);
        write_series("electron_count_weighted", &AggregateSnapshot::electron_count_weighted);
        write_series("ion_count_weighted", &AggregateSnapshot::ion_count_weighted);
        write_series("electron_superparticle_count", &AggregateSnapshot::electron_superparticle_count);
        write_series("ion_superparticle_count", &AggregateSnapshot::ion_superparticle_count);
        write_series("electron_energy_mean_ev", &AggregateSnapshot::electron_energy_mean_ev);
        write_series("electron_energy_min_ev", &AggregateSnapshot::electron_energy_min_ev);
        write_series("electron_energy_max_ev", &AggregateSnapshot::electron_energy_max_ev);
        write_series("ion_energy_mean_ev", &AggregateSnapshot::ion_energy_mean_ev);
        write_series("ion_energy_min_ev", &AggregateSnapshot::ion_energy_min_ev);
        write_series("ion_energy_max_ev", &AggregateSnapshot::ion_energy_max_ev);
        write_series("neutral_atom_energy_mean_ev", &AggregateSnapshot::neutral_atom_energy_mean_ev);
        write_series("ionization_rate_cm3_s", &AggregateSnapshot::ionization_rate_cm3_s);
        write_series("absorbed_power_density_w_m3", &AggregateSnapshot::absorbed_power_density_w_m3);
        write_series("charge_density_min_c_m3", &AggregateSnapshot::charge_density_min_c_m3);
        write_series("charge_density_max_c_m3", &AggregateSnapshot::charge_density_max_c_m3);
        write_series("potential_min_v", &AggregateSnapshot::potential_min_v);
        write_series("potential_max_v", &AggregateSnapshot::potential_max_v);

        // Per-species weighted populations (e-, neutral Kr, Kr+..Kr5+)
        auto write_species_series = [&](const char* name, std::size_t idx) {
            std::vector<double> values;
            values.reserve(snapshots.size());
            for (const auto& s : snapshots) values.push_back(s.species_weighted[idx]);
            if (!write_double_dataset(timeseries_group, name, values, error)) ok = false;
        };
        write_species_series("N_electrons_weighted", 0);
        write_species_series("N_Kr_neutral_weighted", 1);
        write_species_series("N_Kr_ion_1_weighted", 2);
        write_species_series("N_Kr_ion_2_weighted", 3);
        write_species_series("N_Kr_ion_3_weighted", 4);
        write_species_series("N_Kr_ion_4_weighted", 5);
        write_species_series("N_Kr_ion_5_weighted", 6);

        // Bulk neutral Kr reservoir + cumulative ionization counters (per channel).
        {
            std::vector<double> nbuf;       nbuf.reserve(snapshots.size());
            for (const auto& s : snapshots) nbuf.push_back(s.neutral_count);
            if (!write_double_dataset(timeseries_group, "N_Kr_neutral", nbuf, error)) ok = false;
        }
        auto write_cum = [&](const char* name, long long AggregateSnapshot::*member) {
            std::vector<double> v; v.reserve(snapshots.size());
            for (const auto& s : snapshots) v.push_back(static_cast<double>(s.*member));
            if (!write_double_dataset(timeseries_group, name, v, error)) ok = false;
        };
        write_cum("cumulative_ionization_Kr_to_KrIon1", &AggregateSnapshot::cumulative_ionization_q1);
        write_cum("cumulative_ionization_KrIon1_to_KrIon2", &AggregateSnapshot::cumulative_ionization_q2);
        write_cum("cumulative_ionization_KrIon2_to_KrIon3", &AggregateSnapshot::cumulative_ionization_q3);
        write_cum("cumulative_ionization_KrIon3_to_KrIon4", &AggregateSnapshot::cumulative_ionization_q4);
        write_cum("cumulative_ionization_KrIon4_to_KrIon5", &AggregateSnapshot::cumulative_ionization_q5);
    }

    if (config_group >= 0) H5Gclose(config_group);
    if (timeseries_group >= 0) H5Gclose(timeseries_group);
    if (plasma_group >= 0) H5Gclose(plasma_group);
    if (H5Fclose(file) < 0 && ok) {
        error = "failed while closing HDF5 file " + hdf5_path;
        ok = false;
    }
    return ok;
}

}  // namespace

bool Simulation::export_hdf5_timeshots(
    const std::string& hdf5_path, double window_s, double sample_interval_s,
    std::string& error,
    const std::function<void(const Hdf5Progress&)>& progress_callback) {

    sanitize_physical_params();

    if (!is_finite(window_s) || window_s <= 0.0) {
        error = "HDF5 capture window must be greater than zero seconds";
        return false;
    }
    if (!is_finite(sample_interval_s) || sample_interval_s <= 0.0) {
        error = "HDF5 sample interval must be greater than zero seconds";
        return false;
    }
    if (sample_interval_s > window_s) {
        error = "HDF5 sample interval must be less than or equal to the capture window";
        return false;
    }

    const double dt_s = positive_or_default(plasma_params.dt_s, 2.0e-13);
    const double capture_start_time_s = time;
    const double capture_end_time_s = capture_start_time_s + window_s;
    const auto requested_sample_count = static_cast<std::size_t>(
        std::floor(window_s / sample_interval_s + 1.0e-12)) + 1;
    const auto estimated_total_steps = static_cast<long long>(
        std::max(1.0, std::ceil(window_s / dt_s)));

    std::vector<AggregateSnapshot> snapshots;
    snapshots.reserve(requested_sample_count);

    const double wall_start_s = seconds_now();
    double last_progress_wall_s = wall_start_s;
    long long steps_done = 0;

    auto emit_progress = [&](bool force) {
        if (!progress_callback) return;
        const double now_s = seconds_now();
        if (!force && now_s - last_progress_wall_s < 0.15) return;
        last_progress_wall_s = now_s;
        const double elapsed_s = std::max(0.0, now_s - wall_start_s);
        const double step_rate = elapsed_s > 0.0
            ? static_cast<double>(steps_done) / elapsed_s : 0.0;
        double eta_s = -1.0;
        if (step_rate > 0.0 && steps_done < estimated_total_steps) {
            eta_s = static_cast<double>(estimated_total_steps - steps_done) / step_rate;
        }
        progress_callback({
            clamp_value(time - capture_start_time_s, 0.0, window_s),
            window_s, steps_done, estimated_total_steps,
            elapsed_s, eta_s, snapshots.size()
        });
    };

    snapshots.push_back(collect_aggregate_snapshot());
    emit_progress(true);

    for (std::size_t sample_index = 1; sample_index < requested_sample_count; ++sample_index) {
        const double target_time_s =
            capture_start_time_s + static_cast<double>(sample_index) * sample_interval_s;
        while (time + 1.0e-30 < target_time_s) {
            step();
            steps_done++;
            emit_progress(false);
        }
        snapshots.push_back(collect_aggregate_snapshot());
        emit_progress(false);
    }

    while (time + 1.0e-30 < capture_end_time_s) {
        step();
        steps_done++;
        emit_progress(false);
    }

    emit_progress(true);

    if (!write_hdf5_file(hdf5_path, snapshots, params, plasma_params,
                         neutral_background().density_m3,
                         capture_start_time_s, time, window_s, sample_interval_s, error)) {
        return false;
    }

    emit_progress(true);
    return true;
}

}  // namespace demoexcimer
